// FP64, energy-only incident dimers, using the polynomial and parameters of the pinned MBX source.
#include "../full-electrostatics/device_workspace.cuh"

namespace water_dimer {
#include "mbpol_dimer_generated.cuh"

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
