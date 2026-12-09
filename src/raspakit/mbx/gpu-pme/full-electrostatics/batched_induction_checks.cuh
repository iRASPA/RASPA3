// CUDA 12.1-compatible convergence checks. Preserve the first converged FP64 iterate.
#pragma once
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace induction_checks {
struct State {
    double residual, beta;
    int iterations, stopped;
};

struct Statistics {
    unsigned long long calls{}, active{}, scheduled{}, readbacks{};
    ~Statistics() {
        const char* flag=std::getenv("RASPA_MBX_CACHE_STATS");
        if (calls && flag && std::strcmp(flag,"1")==0)
            std::fprintf(stderr,"MBX_GPU_SCF_BATCHED_CHECKS calls=%llu active_iterations=%llu "
                                "scheduled_iterations=%llu host_checks=%llu\n",calls,active,scheduled,readbacks);
    }
};
inline thread_local Statistics statistics;

template<class Steps>
__global__ void begin(Steps* s, double tolerance) {
    s->convergence = {s->r2,0.0,0,!(s->r2>=tolerance)};
}

template<class Steps>
__global__ void finish(Steps* s, double tolerance) {
    auto& state=s->convergence;
    if (state.stopped) return;
    ++state.iterations;
    state.residual=s->next_r2;
    state.stopped=!(s->next_r2>=tolerance);
    if (!state.stopped) {
        state.beta=s->next_r2/s->r2;
        s->r2=s->next_r2;
    }
}

static __global__ void update_direction(int dims, const State* state, const double* r, double* p) {
    const int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<dims && !state->stopped) p[i]=r[i]+state->beta*p[i];
}

template<class Steps,class Iteration>
void solve(Steps* s,double tolerance,int maxiter,Iteration queue,int* iterations,double* residual) {
    begin<<<1,1>>>(s,tolerance);
    State state{};
    unsigned long long queued=0, checks=0;
    // The reference permits iterations numbered 0 through maxiter inclusive.
    const unsigned long long limit=static_cast<unsigned long long>(maxiter)+1;
    while(queued<limit) {
        // The odd first window suits both tested molecules (usually 7 or 11 iterations).
        // Within a pair the second matvec may run on scratch after convergence; the kept iterate is frozen.
        const int window=(queued && limit-queued>=2) ? 2 : 1;
        for(int i=0;i<window;++i) queue();
        queued+=window;
        const auto status=cudaMemcpy(&state,&s->convergence,sizeof(state),cudaMemcpyDeviceToHost);
        if(status!=cudaSuccess) {
            cudaGetLastError();  // (read, so that the next call does not find it)
            throw std::runtime_error(cudaGetErrorString(status));
        }
        ++checks;
        if(state.stopped) break;
    }
    *iterations=state.iterations;
    *residual=state.residual;
    ++statistics.calls;
    statistics.active+=state.iterations;
    statistics.scheduled+=queued;
    statistics.readbacks+=checks;
}
} // namespace induction_checks
