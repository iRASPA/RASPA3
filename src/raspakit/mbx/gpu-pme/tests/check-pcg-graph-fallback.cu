// Run on a CUDA device. A partially recorded iteration must not change its input.
#include "pcg_iteration_graph.cuh"
#include <cstdio>
#include <stdexcept>
__global__ void increment(int* value) { (*value)++; }
struct Plan {
    cudaStream_t selected{};
    void setPlanStream(cudaStream_t s) {selected=s;}
};
int main() {
    setenv("RASPA_MBX_PCG_POLL_INTERVAL","2",1);
    if(pcg_graph::pollInterval()!=2)throw std::runtime_error("unset override did not inherit environment");
    pcg_graph::pollOverride=0;
    if(pcg_graph::pollInterval()!=0)throw std::runtime_error("explicit legacy polling did not override environment");
    pcg_graph::pollOverride=1;
    if(pcg_graph::pollInterval()!=1)throw std::runtime_error("explicit every-step polling did not override environment");
    pcg_graph::pollOverride=-1;
    if(pcg_graph::pollInterval()!=2)throw std::runtime_error("restoring scope did not restore environment");
    std::puts("POLL_PRECEDENCE_PASS env=2 explicit=0,1 restored=2");
    using full_electrostatics::checkCuda;
    int* counter=nullptr;
    checkCuda(cudaMalloc(&counter,sizeof(int)),"allocate test counter");
    checkCuda(cudaMemset(counter,0,sizeof(int)),"clear test counter");
    {
        Plan plan;
        pcg_graph::Iteration graph{"injected-capture-failure"};
        pcg_graph::Key key{1,false,1.,1e-9,1,{}};
        key.buffers[0]=counter;
        unsigned captures=0;
        auto bad=[&](cudaStream_t stream){
            ++captures;increment<<<1,1,0,stream>>>(counter);
            throw std::runtime_error("injected after the first captured kernel");
        };
        if(graph.prepare(key,plan,bad)||graph.prepare(key,plan,bad)||captures!=1||plan.selected)
            throw std::runtime_error("failed graph capture was reused or left a plan bound");
        int value=-1;checkCuda(cudaMemcpy(&value,counter,sizeof(value),cudaMemcpyDeviceToHost),"read untouched counter");
        if(value!=0)throw std::runtime_error("incomplete capture executed a node");
        increment<<<1,1>>>(counter); // uncaptured fallback
        auto good=[&](cudaStream_t stream){++captures;increment<<<1,1,0,stream>>>(counter);};
        ++key.reciprocalGeneration;
        if(!graph.prepare(key,plan,good)||!graph.prepare(key,plan,good)||captures!=2||plan.selected)
            throw std::runtime_error("valid new key failed to capture or was unnecessarily recaptured");
        graph.launch(false);graph.launch(false);
        checkCuda(cudaMemcpy(&value,counter,sizeof(value),cudaMemcpyDeviceToHost),"read replayed counter");
        if(value!=3)throw std::runtime_error("captured work was executed excessively");
        std::puts("CAPTURE_ROLLBACK_PASS before=0 fallback=1 two_replays_total=3");
    }
    checkCuda(cudaFree(counter),"release counter");
}

