#include "mixed_real.hpp"
#include <cuda_runtime.h>
#include <new>

namespace
{
using namespace raspa_mixed_real;
struct DeviceMatrix {
    Row* rows{};
    Pair* pairs{};
    double *input{}, *output{};
    int count{};
    ~DeviceMatrix() {
        cudaFree(rows); cudaFree(pairs); cudaFree(input); cudaFree(output);
    }
};

__global__ void multiply(int n, const Row* rows, const Pair* pairs, const double* input, double* result) {
    const int k=blockIdx.x*blockDim.x+threadIdx.x;
    if (k>=n*3) return;
    const int i=k/3, axis=k%3;
    const auto row=rows[i];
    result[row.base+axis*row.stride]=component(pairs,input,i ? rows[i-1].end : 0,row.end,axis);
}
}  // namespace

extern "C" void* raspa_mixed_real_create(int n, const void* rows, int edges, const void* pairs) noexcept {
    if (n<=0 || n>(INT_MAX-128)/3 || edges<=0 || !rows || !pairs) return nullptr;
    auto* d=new(std::nothrow) DeviceMatrix;
    if (!d) return nullptr;
    d->count=n;
    if (cudaMalloc(&d->rows,n*sizeof(Row))!=cudaSuccess ||
        cudaMalloc(&d->pairs,edges*sizeof(Pair))!=cudaSuccess ||
        cudaMalloc(&d->input,3*n*sizeof(double))!=cudaSuccess ||
        cudaMalloc(&d->output,3*n*sizeof(double))!=cudaSuccess ||
        cudaMemcpy(d->rows,rows,n*sizeof(Row),cudaMemcpyHostToDevice)!=cudaSuccess ||
        cudaMemcpy(d->pairs,pairs,edges*sizeof(Pair),cudaMemcpyHostToDevice)!=cudaSuccess) {
        delete d;
        cudaGetLastError();  // the caller falls back to MBX; do not leave this record for its next launch check
        return nullptr;
    }
    return d;
}

extern "C" int raspa_mixed_real_apply(void* handle, const double* input, double* output) noexcept {
    auto* d=static_cast<DeviceMatrix*>(handle);
    if (!d || !input || !output) return 0;
    const auto bytes=3*d->count*sizeof(double);
    bool done=cudaMemcpy(d->input,input,bytes,cudaMemcpyHostToDevice)==cudaSuccess;
    if (done) {
        multiply<<<(3*d->count+127)/128,128>>>(d->count,d->rows,d->pairs,d->input,d->output);
        done=cudaGetLastError()==cudaSuccess &&
             cudaMemcpy(output,d->output,bytes,cudaMemcpyDeviceToHost)==cudaSuccess;
    }
    if (!done) cudaGetLastError();  // MBX takes this matrix-vector product; clear the record for later checks
    return done;
}

extern "C" void raspa_mixed_real_destroy(void* handle) noexcept {
    delete static_cast<DeviceMatrix*>(handle);
}
