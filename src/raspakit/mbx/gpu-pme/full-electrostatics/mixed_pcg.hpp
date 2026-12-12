#pragma once

#if __has_include("raspa_mixed_real.hpp")
#include "raspa_mixed_real.hpp"
#else
#include "mixed_real.hpp"
#endif
#if defined(__ELF__)
extern "C" void* raspa_mixed_real_create(int, const void*, int, const void*) noexcept __attribute__((weak));
extern "C" int raspa_mixed_real_apply(void*, const double*, double*) noexcept __attribute__((weak));
extern "C" void raspa_mixed_real_destroy(void*) noexcept __attribute__((weak));
#endif
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <utility>
#include <vector>

// MBX arrays are grouped by monomer type, then site, Cartesian axis and
// molecule. Each molecular block is dense, but its components have a stride
// equal to the population of this type. Never use an atom count as this stride.
namespace raspa_mixed_pcg
{
using Vector = std::vector<double>;
using std::size_t;
struct Statistics
{
    bool enabled = false, useGPU = false;
    unsigned long long gpuCalls = 0, gpuFallbacks = 0;
    unsigned long long calls = 0, fallbacks = 0, iterations = 0;
};
inline Statistics& statistics() {
    static thread_local Statistics data;
    return data;
}

struct RealSession {
    void* matrix{};
    Vector output;
    RealSession() = default;
    RealSession(const RealSession&) = delete;
    RealSession& operator=(const RealSession&) = delete;

    template<class Groups, class Tables>
    void initialize(const Groups& groups, const std::vector<size_t>& sites, const Tables& info,
                    size_t dimensions, bool explicitCharges) {
        if (!statistics().useGPU) return;
#if defined(__ELF__)
        raspa_mixed_real::Matrix host;
        if (raspa_mixed_real_create && raspa_mixed_real_apply && raspa_mixed_real_destroy &&
            host.pack(groups, sites, info, dimensions, explicitCharges)) {
            output.resize(dimensions);
            matrix = raspa_mixed_real_create(int(host.rows.size()), host.rows.data(),
                                            int(host.pairs.size()), host.pairs.data());
        }
#endif
        if (!matrix) ++statistics().gpuFallbacks;
    }
    ~RealSession() noexcept {
#if defined(__ELF__)
        if (matrix) raspa_mixed_real_destroy(matrix);
#endif
    }
};
inline RealSession*& activeSession() {
    static thread_local RealSession* active = nullptr;
    return active;
}
struct RealScope {
    RealSession* previous;
    explicit RealScope(RealSession* current) : previous(std::exchange(activeSession(),current)) {}
    ~RealScope() noexcept { activeSession()=previous; }
};
inline bool realField(const Vector& input, Vector& out) {
#if defined(__ELF__)
    auto* session = activeSession();
    if (!session || !session->matrix || session->output.size()!=input.size() || input.size()!=out.size())
        return false;
    if (!raspa_mixed_real_apply(session->matrix, input.data(), session->output.data())) {
        ++statistics().gpuFallbacks;
        return false;
    }
    for (size_t i=0; i<out.size(); ++i) out[i]+=session->output[i];
    ++statistics().gpuCalls;
    return true;
#else
    (void)input;
    (void)out;
    return false;
#endif
}

struct Block {
    size_t base, stride, dim;
    Vector lower;
    bool factor() {
        for (size_t i = 0; i < dim; ++i) {
            for (size_t j = 0; j <= i; ++j) {
                double v = lower[i * dim + j];
                for (size_t k = 0; k < j; ++k)
                    v -= lower[i * dim + k] * lower[j * dim + k];
                if (i == j) {
                    if (!(v > 1.e-10) || !std::isfinite(v)) return false;
                    lower[i * dim + i] = std::sqrt(v);
                } else {
                    lower[i * dim + j] = v / lower[j * dim + j];
                }
            }
        }
        return true;
    }
    void apply(const Vector& r, Vector& z) const {
        for (size_t i = 0; i < dim; ++i) {
            double v = r[base + stride * i];
            for (size_t j = 0; j < i; ++j) v -= lower[i * dim + j] * z[base + stride * j];
            z[base + stride * i] = v / lower[i * dim + i];
        }
        for (size_t i = dim; i-- > 0;) {
            double v = z[base + stride * i];
            for (size_t j = i + 1; j < dim; ++j) v -= lower[j * dim + i] * z[base + stride * j];
            z[base + stride * i] = v / lower[i * dim + i];
        }
    }
};

struct Preconditioner {
    std::vector<Block> blocks;
    // fill receives the first molecule, first site, molecule within the type
    // and the destination block. It sets only off-diagonal terms below the diagonal.
    template<class Groups, class Fill>
    bool build(const Groups& groups, const std::vector<size_t>& sites, size_t dimension, Fill&& fill) {
        blocks.clear();
        size_t mon = 0, site = 0;
        if (!dimension || dimension % 3) return false;
        for (const auto& group : groups) {
            const size_t count = group.second;
            if (!count || count > sites.size() - mon) return false;
            const size_t ns = sites[mon];
            // Protect the cubic factorization on large monomers. A declined
            // request leaves the existing native CG iteration untouched.
            if (!ns || ns > 64 || ns > (dimension / 3 - site) / count) return false;
            const size_t d = 3 * ns;
            for (size_t m = 0; m < count; ++m) {
                if (sites[mon + m] != ns) return false;
                Block block{3 * site + m, count, d, Vector(d * d, 0.)};
                for (size_t i = 0; i < d; ++i) block.lower[i * d + i] = 1.;
                if (!fill(mon, site, m, block) || !block.factor()) return false;
                blocks.push_back(std::move(block));
            }
            site += ns * count;
            mon += count;
        }
        return 3 * site == dimension && mon == sites.size();
    }
    void apply(const Vector& r, Vector& z) const {
        for (const auto& b : blocks) b.apply(r,z);
    }
};

inline double dot(const Vector& a, const Vector& b) {
    return std::inner_product(a.begin(), a.end(), b.begin(), 0.);
}

// Optional PCG uses the original A and b. Even the final residual is evaluated
// against that operator. On failure leave the native initial iterate unchanged.
template<class Operator>
bool solve(const Preconditioner& M, const Vector& b, const Vector& initialResidual,
           double squaredTolerance, size_t maxit, Operator&& matvec, Vector& solution, size_t& steps) {
    const size_t n = b.size();
    steps = 0;
    if (!n || n != solution.size() || n != initialResidual.size() || !(squaredTolerance > 0.) ||
        !std::isfinite(squaredTolerance) || M.blocks.empty()) return false;
    Vector x(solution), r(initialResidual), z(n), p(n), ap(n);
    double oldRho = 0.;
    for (;;) {
        const double rr = dot(r,r);
        if (!std::isfinite(rr)) return false;
        if (rr < squaredTolerance) {
            // Final residual always uses the native MBX real-space operator.
            RealScope native(nullptr);
            matvec(x,ap);
            for (size_t i = 0; i < n; ++i) r[i] = b[i] - ap[i];
            if (!(dot(r,r) < squaredTolerance)) return false;
            solution.swap(x);
            return true;
        }
        if (steps == maxit) return false;
        M.apply(r,z);
        const double rho = dot(r,z);
        if (!(rho > 0.) || !std::isfinite(rho)) return false;
        const double beta = steps ? rho / oldRho : 0.;
        for (size_t i = 0; i < n; ++i) p[i] = z[i] + beta * p[i];
        matvec(p,ap);
        const double curvature = dot(p,ap);
        if (!(curvature > 0.) || !std::isfinite(curvature)) return false;
        const double alpha = rho / curvature;
        for (size_t i = 0; i < n; ++i) {
            x[i] += alpha * p[i];
            r[i] -= alpha * ap[i];
        }
        oldRho = rho;
        ++steps;
    }
}
}  // namespace raspa_mixed_pcg

#ifdef RASPA_MIXED_PCG_DEFINE_API
extern "C" int raspa_mbx_set_mixed_pcg(int enable) noexcept {
    auto& s=raspa_mixed_pcg::statistics();
    const int old=s.enabled ? (s.useGPU ? 2 : 1) : 0;
    s.enabled=enable!=0;
    s.useGPU=enable==2;
    return old;
}
extern "C" unsigned long long raspa_mbx_mixed_pcg_gpu_calls() noexcept {
    return raspa_mixed_pcg::statistics().gpuCalls;
}
extern "C" unsigned long long raspa_mbx_mixed_pcg_gpu_fallbacks() noexcept {
    return raspa_mixed_pcg::statistics().gpuFallbacks;
}
extern "C" unsigned long long raspa_mbx_mixed_pcg_calls() noexcept {
    return raspa_mixed_pcg::statistics().calls;
}
extern "C" unsigned long long raspa_mbx_mixed_pcg_fallbacks() noexcept {
    return raspa_mixed_pcg::statistics().fallbacks;
}
extern "C" unsigned long long raspa_mbx_mixed_pcg_iterations() noexcept {
    return raspa_mixed_pcg::statistics().iterations;
}
#endif
