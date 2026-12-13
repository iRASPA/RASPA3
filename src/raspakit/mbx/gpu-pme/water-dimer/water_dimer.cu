// FP64 MB-pol dimer energies, Cartesian derivatives and virials from the pinned MBX source.
#include <algorithm>
#include <cmath>
#include "../full-electrostatics/device_workspace.cuh"

namespace water_dimer {
#define RASPA_WATER_DIMER_DERIVATIVES
#include "mbpol_dimer_generated.cuh"
#undef RASPA_WATER_DIMER_DERIVATIVES
#include "water_dimer_gradient.cuh"

struct Workspace {
    full_electrostatics::Buffer<double> first, second, energies;
    unsigned long long calls{}, dimers{};
    ~Workspace() {
        const char* setting = std::getenv("MBX_GPU_WATER_2B_STATS");
        if (setting && std::strcmp(setting,"1")==0)
            std::fprintf(stderr,"MBX_GPU_WATER_2B batches=%llu dimers=%llu\n",calls,dimers);
    }
};

__global__ void energies(int n, const double* first, const double* second, double* values) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if (i<n) values[i]=dimer(first+9*size_t(i),second+9*size_t(i));
}
// MBX derivative temporaries use a structure of arrays in each warp so each
// instruction accesses contiguous storage across active dimers.
__global__ void derivative_rows(unsigned int n, const double* xyz, double* scratch, double* rows) {
    const unsigned int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    double* lane = scratch + (i / 32) * 32 * gradient_slots + i % 32;
    dimer_derivatives(xyz + 18 * i, lane, rows + 28 * i);
}
} // namespace water_dimer

extern "C" void mbx_gpu_water_dimer_energies(int n, const double* first, const double* second, double* values) {
    if (n<=0) return;
    auto& w = full_electrostatics::workspace<water_dimer::Workspace>();
    w.first.upload(first,9*size_t(n));
    w.second.upload(second,9*size_t(n));
    w.energies.reserve(n);
    water_dimer::energies<<<(size_t(n)+63)/64,64>>>(n,w.first.p,w.second.p,w.energies.p);
    full_electrostatics::checkCuda(cudaGetLastError(),"launch MB-pol dimer kernel");
    full_electrostatics::checkCuda(cudaMemcpy(values,w.energies.p,n*sizeof(double),cudaMemcpyDeviceToHost),
                                   "read MB-pol dimer energies");
    ++w.calls;
    w.dimers+=n;
}

// Coordinates have been imaged by MBX before entry. Return 0 on success,
// 1 for invalid arguments, 2 for a CUDA error and 3 for nonfinite output.
extern "C" int raspa_gpu_water_dimer_batch_gradient_virial(unsigned int count, const double* xyz, double* rows) {
    if (!count) {
        int devices = 0;
        if (cudaGetDeviceCount(&devices) == cudaSuccess && devices > 0) return 0;
        cudaGetLastError();
        return 2;
    }
    if (!xyz || !rows) return 1;
    struct DerivativeWorkspace {
        full_electrostatics::Buffer<double> xyz, scratch, rows;
    };
    try {
        auto& w = full_electrostatics::workspace<DerivativeWorkspace>();
        constexpr std::size_t batch_limit = 2048;
        std::size_t first = 0;
        while (first < count) {
            const std::size_t n = std::min<std::size_t>(count - first, batch_limit);
            w.xyz.upload(xyz + 18 * first, 18 * n);
            w.scratch.reserve(((n + 31) / 32) * 32 * water_dimer::gradient_slots);
            w.rows.reserve(28 * n);
            water_dimer::derivative_rows<<<(n + 63) / 64, 64>>>(static_cast<unsigned int>(n), w.xyz.p, w.scratch.p, w.rows.p);
            full_electrostatics::checkCuda(cudaGetLastError(), "launch MB-pol dimer derivatives");
            double* out = rows + 28 * first;
            full_electrostatics::checkCuda(cudaMemcpy(out, w.rows.p, 28*n*sizeof(double), cudaMemcpyDeviceToHost),
                                           "read MB-pol dimer derivatives");
            if (!std::all_of(out, out + 28 * n, [](double v) { return std::isfinite(v); })) return 3;
            first += n;
        }
        return 0;
    } catch (const std::exception&) {
        cudaGetLastError();
        return 2;
    }
}
